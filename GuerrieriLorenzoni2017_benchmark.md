# Guerrieri–Lorenzoni (2017): steady states and the flexible-price transition

I tested the flexible-price example on a reduced grid. **Standard shooting ran for 30 min 11 s and reached the 1,000-iteration limit with a bond-market residual of 0.018540**, about 185 times the `1e-4` tolerance. Anderson had a smaller residual at the same iteration count available for both methods. I stopped Anderson at iteration 435 while it was still above tolerance. Both steady states also missed their market-clearing target.

### Steady states

I recomputed aggregate bond holdings from the stationary distribution at each returned interest rate. The signed residual is aggregate holdings minus bond supply, `A − B`, with `B = 2.6712`. Each runtime covers one stationary-equilibrium solver call, with the GPU synchronized at both ends. The independent residual check is outside the timer.

| Steady state | Runtime before Anderson | Runtime before shooting | Quarterly interest rate | Signed bond residual in both runs | Within `1e-4`? |
|---|---:|---:|---:|---:|---|
| Initial | 5.12 s | 3.99 s | 0.664688% | −0.000156026 | No |
| Final | 3.21 s | 3.17 s | 0.439317% | −0.000779088 | No |

The toolkit warned about both residuals, and my checks reproduced their magnitudes. The household value-function routine also issued its advisory about global convergence with `vfoptions.postGI=1`.

### Flexible-price transition

I used those two approximate steady states as endpoints. The convergence statistic is the largest absolute bond-market residual, `max |A′ − B′|`, across quarters 1–149. Quarter 150 is fixed.

| Method | Iterations observed | Last maximum residual | Runtime and outcome |
|---|---:|---:|---|
| Anderson acceleration | 435 | 0.001489 | Interrupted before the solver timer returned |
| Standard shooting | 1,000 | 0.018540 | 1,811.22 s (30 min 11 s). Toolkit warned that it reached `maxiter` without convergence. |

Anderson started at `0.811102`. Its best logged residual was `0.001113` at iteration 397, about 11 times the target. Over the last 50 iterations the residual ranged from `0.001113` to `0.001614`. This establishes that the run missed tolerance through iteration 435. Eventual convergence is still open.

Both methods began at `0.811102`. At iteration 435, shooting’s residual was `0.063036` and Anderson’s was `0.001489`. The interrupted Anderson batch ran for **13 min 26 s** including setup and both steady states. Its solver-only time is unavailable. I timed shooting in a fresh MATLAB session with Anderson disabled and synchronized the GPU before and after the shooting call. The 1,811.22 s excludes setup, simulation and figures.

I also checked the price path that shooting returned. The toolkit evaluates the residual and then updates prices on the last unsuccessful iteration. Using the resulting policy and distribution paths, I recomputed the largest absolute bond-market gap as **0.018384 in quarter 6** (signed gap −0.018384). Both the last evaluated iterate and the returned path therefore miss tolerance. [Shooting update](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/TransitionPaths/InfHorz/TransitionPath_InfHorz_shooting.m#L285)

The shooting-only script finished through Figure 7 without a MATLAB error. I verified 149 finite transition residuals, 150 finite quarterly rates, 10,000 agents in the last Figure 6 panel, and 150 finite values in the Figure 7 employment series. The figures use the path returned at the iteration cap.

### Compatibility with the tested toolkit revision

The steady-state calls used the argument order in the installed toolkit. Both returned equilibrium prices and warned about the size of the residual. The flexible-price `TransitionPath_InfHorz` call also used the current argument order and entered the Anderson solver. The example sets `weightscheme=1`, but the toolkit’s shooting-map setup resets that field to zero for these methods. The bond update factor used here comes from `howtoupdate`. [Transition solver](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/TransitionPaths/InfHorz/TransitionPath_InfHorz.m) · [Shooting-map setup](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/Optimization/setupGEnewprice3_shooting.m#L43)

I corrected all 12 calls to the following three routines after the flexible-price solve. The original example passed `simoptions` in the position now occupied by `transpathoptions`. This made the routines fall back to simulation defaults, which disable grid interpolation and set the Figure 6 panel size to 1,000. Passing both option structures preserves the example’s interpolation setting and its requested 10,000 agents per panel.

| Routine | End of the call with this toolkit revision |
|---|---|
| [AgentDistOnTransPath_InfHorz](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/StationaryDist/TransPath/AgentDistOnTransPath_InfHorz.m#L1) | `..., T, Params, transpathoptions, simoptions)` |
| [EvalFnOnTransPath_AggVars_InfHorz](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/EvaluateFnOnAgentDist/TransPath/EvalFnOnTransPath_AggVars_InfHorz.m#L1) | `..., d_grid, a_grid, z_grid, transpathoptions, simoptions)` |
| [SimPanelValues_TransPath_InfHorz](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/SimulateTimeSeries/TransPath/SimPanelValues_TransPath_InfHorz.m#L1) | `..., FnsToEvaluate, Params, transpathoptions, simoptions)` |

The shooting-only run exercised these corrected calls after the solver returned. Their position in the script rules them out as an explanation for either solver’s residual history. The original example also uses `transpathoptions.tolerance` in the sticky-wage section. This toolkit revision explicitly rejects that field and directs callers to `toleranceGEcondns`. Both flexible-price runs used the supported field. [Original sticky-wage setting](https://github.com/vfitoolkit/VFItoolkit-matlab-examples/blob/938407259b4bd92dec9763e218e972d7cfbfe340/HeterogeneousAgentModels/GuerrieriLorenzoni2017_Example.m#L516) · [Toolkit check](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/TransitionPaths/InfHorz/TransitionPath_InfHorz.m#L119)

### Reproduction settings

I used MATLAB R2026a Update 5 and one NVIDIA GeForce RTX 5080 Laptop GPU. I changed the example directly from 401 to **101 asset points** and from 51 to **31 labor points**, retained all **13 income states**, **25 interpolation points**, and **150 quarters**, and removed the sticky-wage section. These are single-run measurements. [Examples revision `9384072`](https://github.com/vfitoolkit/VFItoolkit-matlab-examples/blob/938407259b4bd92dec9763e218e972d7cfbfe340/HeterogeneousAgentModels/GuerrieriLorenzoni2017_Example.m)

Set `transitionSolver` at the top of the script to `"shooting"` (default, `GEnewprice=3`), `"anderson"` (`GEnewprice=2`), or `"both"`. With `"both"`, Anderson runs first, both solvers use the same initial guess, and the figures use the shooting path. Both methods use the example’s update rule `{'ZeroNetAssets','r',0,0.0001}` and `toleranceGEcondns=1e-4`. Anderson used the toolkit defaults for Type II, memory 5, and the transition safeguard off. [Benchmark script](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/master/HeterogeneousAgentModels/GuerrieriLorenzoni2017_Example.m) · [Toolkit revision `52e7f681`](https://github.com/vfitoolkit/VFIToolkit-matlab/tree/52e7f681f3737090fb50ed059116dfb53beafa5a)
