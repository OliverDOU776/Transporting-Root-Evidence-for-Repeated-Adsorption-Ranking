# RUPTURA-derived FastIAST adapted to finite PWL

This baseline is an independent **pressure-space Newton algorithm**, translated from pinned upstream source and adapted to the campaign's declared curve and score contracts. It is **not an unmodified RUPTURA comparison**. The initial implementation was a compile-only source task; its original README is preserved under `provenance/baseline_README_source_stage.md`. Subsequent P02 executed the unchanged upstream solver on its supplied ten-component input and six added analytic cold/warm fixtures. P09 validates both adapter methods within the final 9,694-check suite and the locked-output replay. P10/P11/P12 supply final-source timing comparisons; fallback remains charged and explicitly reported.

## Provenance

- Official repository: https://github.com/iRASPA/RUPTURA
- Immutable revision: `96ed683f593bf832f2871d86f67272a97e74b3ce`.
- Acquisition: `ruptura_acquisition.json`; unchanged tree: `RUPTURA_original/`.
- Archive SHA256: `e3593804c15e2b9f0ebd783c53ddca277ef7f9f5da61ca6facf73419a319cd7b`.
- Original algorithm: [`src/mixture_prediction.cpp`, lines 187–346](https://github.com/iRASPA/RUPTURA/blob/96ed683f593bf832f2871d86f67272a97e74b3ce/src/mixture_prediction.cpp#L187-L346).
- MIT copyright and full permission notice retained in `RUPTURA_LICENSE.md` and in the unchanged source tree.
- The upstream analytic-model enum is `src/isotherm.h:44–60`; it does not supply the campaign's PWL representation.

## Preserved algorithm

For two positive components, `G0=Pi0(p0)-Pi1(p1)`, `G1=f0/p0+f1/p1-1`. Jacobian entries are `A=q0/p0`, `B=-q1/p1`, `C=-f0/p0²`, `D=-f1/p1²`. Elimination `D-=CB/A; G1-=CG0/A`, then `delta1=G1/D; delta0=(G0-delta1 B)/A`, exactly specializes upstream lines 228–272. Update `p_i-=delta_i`, replacing nonpositive proposals by half the previous pressure (274–284). Upstream checks sample spreading-pressure standard deviation below `1e-13` and composition-normalization error below `1e-10`; the iteration cap is 50 (286–306). The adapter preserves these stopping criteria and cap, but does not treat a capped unconverged return as a valid score.

Cold initialization retains `psi0=sum y_i Pi_i(P)` and inverse-to-pure-pressure (209–220) wherever supported. Warm initialization retains the previous pressure pair (200–205); accepted Newton calls cache the actual Newton pressure pair. The returned adsorbed fraction is normalized as upstream does (313–330). We do not compute component total loadings (332–339), because selectivity depends only on the adsorbed fractions. The independent baseline and the shared scalar comparator must request the same output contract.

Upstream `sortComponents` (1416–1445) reorders analytic explicit-isotherm paths, and otherwise rotates the designated carrier position. This adapter has no carrier gas and keeps the caller's component order. Binary equations are unchanged under consistent relabeling; component-order floating-point effects are not claimed bitwise identical to upstream.

## Explicit adaptations

1. **Model semantics:** all `q`, `Pi`, and inverses are delegated to the same positive PWL+origin, finite-support backend used by the scalar solver. No fit, extrapolation, saturation extension, or independent integral approximation is added. Caller first applies the identical supported-root test.
2. **Initialization:** evaluate each cold-start `Pi` at `min(P,M_i)` and clip initial `psi` to `min(cap_i)` where the upstream initialization leaves the declared domain. These events increment `initialization_adjustments`.
3. **Upper-domain safeguard:** an above-maximum Newton proposal becomes halfway between the old pressure and that maximum. Upstream's negative-proposal halving is preserved. Counts are separate. The adapter never evaluates an above-maximum proposal.
4. **Arithmetic:** `long double` matches the shared engine; upstream uses `double`. Use the same compiler flags for both methods, without upstream makefile's `-ffast-math`. This is an algorithm adaptation, not a bitwise replica.
5. **Score accuracy:** upstream residual convergence alone is insufficient for the campaign score contract. The caller supplies the required `score_tolerance` (current matched protocol `1e-12`; never hardcoded in the solver). After upstream convergence, two residual evaluations under the shared precision policy check opposite strict signs around a narrow local score interval. There is no extra root iteration in this validation. The accepted interval width satisfies `tol*max(1,abs(lower))*1.001`, matching the shared solver's numerical contract. These are numerical bounds, not formal interval-arithmetic guarantees.
6. **Fallback:** invalid initialization, singular/nonfinite Newton, 50-step exhaustion, or score-validation failure invokes the caller's matched robust scalar solver. The adapter retains `fallback_count` and a reason histogram internally; the public wrapper exports aggregate fallback counters, not the full reason histogram. This reporting limit is explicit. Upstream does not make this automatic fallback; its separate nested-bisection option is a different selected method.
7. **Boundary/ties:** the final engine dispatches the existing near-support band directly to its original-coordinate binary128 solver before a Newton attempt, separately counting `ruptura_boundary_fallbacks`. This repairs the P08 rounded-partial-pressure endpoint failure. Other score-validation failures invoke the shared scalar solver. The shared kth shell and canonical strict-winner polishing remain outside the adapter; no separate ranking/tie policy is implemented.

## Interface and accounting

`ruptura_finite_pwl.hpp` exports `solve_binary(Input, WarmState*, Stats&, eval, inverse, residual, fallback)`. `integration_example.inc` shows callback wiring to the shared engine. Pass `nullptr` to disable warm starts. Otherwise allocate one `WarmState` per ordered candidate pair and immutable curve version. `cache_key` must identify that pair/version uniquely; changing query pressure/composition is precisely the allowed warm-start reuse. Clear caches between independent cold trials and disclose any continuous query order.

`Input` includes two partial pressures, two maximum pressures, two cap values, the matched score tolerance, and a cache key. `eval(i,p)` returns `.pi,.q`. `inverse(i,psi)` returns `InverseResult{pressure,actual_probe_count}`. `residual(x)` evaluates `Pi0(f0/x)-Pi1(f1/(1-x))` using exactly the shared scalar solver precision policy: ordinary long double; the final caller bypasses this adapter entirely in the same near-support band. Mandatory binary128 validation of every independent-baseline candidate would impose an unmatched cost and is not required. `fallback()` returns `Result{score,lower,upper,x}` and must enforce the same score contract. Its exceptions propagate and are counted; failure is never silently converted into a result.

Every fused `eval` call counts one Pi probe, each inverse reports its actual probes, and each validation residual counts two Pi probes at the shared precision. All callbacks must also update the main engine's authoritative counters. **Do not sum adapter diagnostic probes into already-counted backend probes.** Fallback probes and iterations stay in main backend counters, and Newton iterations are added once. A pressure-Newton attempt and its optional fallback are two solver attempts; report `attempts` and `fallback_count` separately even if another aggregate uses a different naming convention.

`total_seconds` includes initialization, inverse calls, Newton, validation, and fallback. `fallback_seconds` is a subset, never an additional elapsed time to sum into total. External query wall time remains the main timing measure and must include common support checks, candidate-ordering work, all shell refinement, selection, and warm-cache handling. Warm-start speed must include construction/reset costs according to the same amortization policy for both baselines.

## Historical compile-only check and completed gates

The initial source-only task executed:

```sh
g++ -std=c++17 -Wall -Wextra -Wconversion -Wshadow -Werror \
  -fsyntax-only campaign3/baselines/compile_adapter.cpp
```

Exit status 0. The harness instantiates the callback API but is never executed. No numerical correctness claim follows from this check.

The original-source execution gate is retained in P02. The final P09 suite includes cold/history support neighbors, independent Decimal references, kth-shell and strict-winner fixtures, and both adapter modes. The locked replay preserves all original accepted histories. The adapter is a hybrid whenever fallback occurs; elapsed time includes inverse lookup, Newton, validation, fallback, common support, output selection and cache reset. P08 failures and the prospective repair remain archived. These checks establish finite numerical agreement, not formal floating-point containment or unchanged-upstream performance.
