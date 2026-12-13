# Guerrieri–Lorenzoni (2017) flexible-price transition

With the VFI Toolkit on the MATLAB path, open **`HeterogeneousAgentModels/GuerrieriLorenzoni2017_Transition.m`** and press **Run**. The script constructs the model from the calibration, computes both steady states and solves the 150-quarter transition. It plots the quarterly interest rate and leaves the `steadyStates` and `transition` tables in the workspace. This example uses a supported GPU. [Main script](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/gl2017-anderson/HeterogeneousAgentModels/GuerrieriLorenzoni2017_Transition.m)

## Results from a clean run

I ran the script in a fresh MATLAB process and empty working directory with VFI Toolkit `52e7f681`, MATLAB R2026a and an NVIDIA GeForce RTX 5080 Laptop GPU. It computed the equilibrium from the calibration and its own initial rate guess.

| Calculation | Quarterly interest rate | Signed excess demand for bonds | Wall time |
|---|---:|---:|---:|
| Initial steady state | 0.0071124 | −0.0000087152 | 4.04 s |
| Final steady state | 0.0046000 | +0.000014657 | 10.92 s |
| Transition, worst quarter (14) | Varies by quarter | **−0.0000802910** | **493.57 s (8 min 14 s)** |

All 149 transition markets and both stationary equilibria satisfied the absolute tolerance of `0.0001`. Maximum absolute excess demand was 0.405802 at the initial guess and 0.002669 after the first rate update pass. The transition time includes constructing both response matrices and excludes the separate final check and plot.

At the returned prices, the independently evaluated aggregate agreed with direct aggregation of household bond choices to `1.78e-15`. Those choices agreed with next-quarter holdings to `2.23e-15`, and the maximum probability-mass error was `1.60e-14`. These checks establish market clearing on the specified discretization.

## How the script computes equilibrium

1. The borrowing limit tightens from 1.6005 to 0.8767 in six quarterly steps. The asset grid includes all seven limits and the 101 original coarse nodes. Households have 255 interior bond choices per interval and 301 hours choices. For each bond choice the return function finds the best hours choice using concavity in hours.
2. At each stationary trial rate, the toolkit solves the household problem and computes the stationary distribution. Bisection finds rates at which the absolute difference between aggregate bond holdings and government bond supply is below `1e-4`.
3. The first guess for the transition is a straight line between those two rates. For each trial path, households solve backward from the final value function and the distribution evolves forward from the initial stationary distribution. Excess demand in quarter `t` is newly chosen bonds less bonds issued.
4. The toolkit’s safeguarded Type II Anderson solver updates the interest rates. The example measures how a rate change affects bond demand across dates and uses a regularized least-squares correction. It first adjusts the broad shape of the rate path, then measures individual responses around quarters that still miss tolerance. Every update is judged on all 149 markets. The terminal rate is fixed.
5. The script evaluates the returned prices again, compares its direct aggregation with the toolkit’s aggregate evaluator, and compares newly chosen bonds with holdings in the following quarter. The terminal row of `transition.ExcessBondDemand` is `NaN` because quarter 150 supplies the boundary condition.

## Earlier diagnostics

The no-shock tests held each economy at its own stationary rate and borrowing limit for 150 quarters. On the original grid, first-quarter bond choices reproduced the corresponding stationary policy wherever household mass was positive. Both stationary equilibria already missed tolerance. Near the initial stationary rate, excess demand jumped from −0.000156 to +0.002173. Near the final rate it jumped from −0.000378 to +0.000472.

| Choices per household on the aligned asset grid | Initial steady-state excess bond demand | Final steady-state excess bond demand |
|---|---:|---:|
| 31 hours, 25 interior bond points | −0.000121 | −0.000117 |
| 31 hours, 101 interior bond points | −0.0000493 | +0.000412 |
| 301 hours, 255 interior bond points | −0.00000872 | +0.0000147 |

Including the borrowing limit as a coarse node eliminated the measured discrepancy between chosen bonds and holdings carried forward in quarter 6 of the saved shooting run. The no-shock distribution drifts with the refined choices and `1e-12` distribution tolerance were below `3e-11` in total variation. The original tax formula uses unemployment of 0.0607. The transition probabilities imply 0.06100287, a difference in benefit financing of 0.00005058 per household per quarter. The main script retains the example’s fiscal calibration.

An earlier Anderson experiment started from a saved shooting guess. The fixed scalar rate update stalled at a maximum residual of 0.002169. Accounting for cross-quarter responses and then adjusting six late rates brought that run to 0.000097866 in quarter 148. The earlier rate path remains available as a comparison. The archived note includes the stage runtimes, exhaustive household checks, fiscal sensitivity, and the exact driver and inputs used for that experiment. [Archived diagnostics and reproduction instructions](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/64e81b81f80d6cd971f98d8ae2e50c1d7d85e131/GuerrieriLorenzoni2017_anderson.md) · [Earlier certified rate path](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/gl2017-anderson/HeterogeneousAgentModels/GuerrieriLorenzoni2017_anderson_path.csv)
