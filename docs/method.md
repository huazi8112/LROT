# From two sections to a transport plan

[Overview](../README.md) · [中文](method_zh.md) · [Input guide](../data/README.md) · [Example fits](../revision_analyses/prior/README.md)

## Prepare a pair of sections

Let A be the source and B the target. Rows of the expression arrays correspond to spots, and the two coordinate columns must follow the same spot order. Both sections must use the same ordered list of unique genes. The direction matters because the prior evaluates ligands in A against receptors in B.

For a study case, use its recorded gene order, coordinate units, transformations, sampling indices, precision and seed. [Input identities](../data/input_files.json) and [cortical sample aliases](../data/dlpfc_sample_aliases.json) identify the files. The mouse perturbation uses one measured expression dataset with generated coordinates and imposed transformations. The breast case uses Block A, sections 1 and 2. The [preprocessing guide](revision_usage_notes.md) describes the all-gene cortical scan and the matched breast-cancer masks.

## Choose the prior and the expression mask

The [workbook reader](../revision_analyses/prior/priors.py) checks the ordered full and reduced lists in [File S1](../supplementary_files/LROT_Supplementary_Tables_S11_S12.xlsx). It keeps the expression exclusion list fixed when an LR entry is removed. Weights encode manually specified compatibility. The [evidence summary](lr_resources.md) documents the biological support for individual entries and the limits of the manual weights.

The recommended interface requires at least one gene outside the full LR mask. Some historical drivers fall back to all genes when gene metadata are unavailable or no other features remain. Use the driver named for the case. The full and reduced fits use the same solver and expression features.

## Construct the three costs

| Component | Calculation |
|---|---|
| Expression | Compute cosine distances between the expression vectors remaining after feature exclusion. Divide by the maximum distance with the implementation's numerical guard. |
| Directed LR compatibility | Sum the products of source ligand expression, target receptor expression and the pair weight over available pairs. Min–max normalize the scores to obtain `S`. For a nonconstant channel, normalize `-log(S + 1e-4)` by its guarded maximum. A constant channel contributes zero cost. |
| Geometry | Compute squared Euclidean distances within A and within B. Normalize each matrix by its guarded maximum. At each update, recalculate the GW cost, including the cross term `-2 * D_A @ P @ D_B.T`, and normalize it again. |

The [numerical core](../provenance/numerical_validation_snapshot/code/lrot_core.py) combines the normalized costs at the current transport plan `P`.

```text
C = alpha * C_expr + gamma * C_LR + (1 - alpha) * beta * C_GW(P)
lambda = reg_ot + beta * reg_gw
```

Here `lambda` is the effective entropy regularization strength. The log offset in the LR cost is a separate constant. The default coefficients in `fit_recommended` are 0.50 for expression, 0.10 for LR and 0.15 for geometry. Their contributions also depend on the cost matrices and the current plan.

## Fit and check the plan

[bind](../paper_protocol/binding.py) verifies the [source hashes](../paper_protocol/source_binding.json) and selects the numerical implementation under [provenance/](../provenance/numerical_validation_snapshot/code/). The root-level `lrot_core.py` supports legacy runs. For cases with a precomputed input identity, `solve_locked` also checks the inputs and parameters.

1. Initialize the plan as the outer product of the two uniform marginal vectors.
2. Update the geometry cost and solve the balanced, entropy-regularized transport subproblem at fixed cost. The initial [scaling routine](../provenance/numerical_validation_snapshot/code/lrot_numerics.py) runs for up to 1,000 steps and checks residuals every ten steps. It tests absolute and relative marginal tolerances of `1e-8` and `1e-5`.
3. If scaling fails either tolerance or the reconstructed plan fails its checks, the [dual solver](../provenance/numerical_validation_snapshot/code/lrot_numerics_certified.py) computes a warm start and runs L-BFGS-B. It applies a feasibility correction only when the change in mass and the dimensionless duality gap satisfy the prescribed bounds. It checks the final plan for finite, nonnegative entries and both marginal tolerances.
4. From the seventh outer update, the wrapper accepts a successful inner step when the relative change in the plan falls below `1e-5`. If the default 200-update run reaches its outer limit, the [wrapper](../paper_protocol/archived_wrapper.py) clears the dual cache and restarts once with a limit of 1,000. Other experiments use the caps in their configurations.

The returned `loss` is a diagnostic sequence. Read the acceptance flag and marginal checks in the run records before interpreting a plan. The fixed-cost subproblem has a unique solution. Outer convergence gives a stopping criterion without a global optimality guarantee.

## Map and evaluate

Normalize each row of the accepted plan to get target weights for one source spot. Multiplying by B's coordinates gives the barycentric projection into B. For the reverse projection, normalize columns and transpose. Stacking sections requires composing the pairwise projections in the recorded order.

| Quantity | Interpretation |
|---|---|
| Row entropy | Dispersion of the target weights for each source spot. A more concentrated row may still point to the wrong region. |
| Layer vote | Sum the row weights by target layer. The largest sum is a ranking score and its layer is the prediction. Target annotations are required. |
| Soft label accuracy / adjusted Rand index | Compare the vote predictions with source annotations. These scores assess label agreement. |
| Same-label mass | Fraction of transported mass connecting equal labels. This uses both sets of annotations. |
| Maximum-mass match | Use the target with the largest individual weight in each row. |
| Coordinate nearest neighbour | Find the closest original target coordinate after projecting the source. |

For the single-class label convention and unlabelled cases, see [scoring details](revision_usage_notes.md). Ranking scores are uncalibrated. For comparisons with external methods, consult the [comparator protocols](comparator_verification.md).

## Reuse results

Choose a fresh output directory outside the repository. Record inputs, parameter values, seeds, environment, source hashes and all solver attempts. The [figure commands](figure_entrypoints.md) distinguish archived image export from drawing a supported panel with saved inputs. [Study analyses](../revision_analyses/README.md) identify tasks that fit a new plan.
