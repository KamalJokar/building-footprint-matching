
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def solve_fractional_lp(candidates, constraints):
    """
    Solve the fractional relaxation of the tree-constrained
    maximum-weight matching problem.

    Candidate indices refer to positions in the current candidate list.
    Original edge IDs are preserved in the candidate dictionaries.

    The RHS of each path constraint is read from its "rhs" field.
    Missing RHS values default to 1.0.
    """
    edge_count = len(candidates)
    constraint_count = len(constraints)

    if edge_count == 0:
        return {
            "success": True,
            "x": np.array([], dtype=float),
            "objective": 0.0,
            "message": "No candidate edges.",
        }

    objective = -np.array(
        [edge["weight"] for edge in candidates],
        dtype=float,
    )

    rows = []
    columns = []

    for row_index, constraint in enumerate(constraints):
        for edge_index in constraint["candidate_indices"]:
            if not 0 <= edge_index < edge_count:
                raise ValueError(
                    f"Invalid candidate index: {edge_index}"
                )

            rows.append(row_index)
            columns.append(edge_index)

    data = np.ones(len(rows), dtype=float)

    matrix = coo_matrix(
        (data, (rows, columns)),
        shape=(constraint_count, edge_count),
    ).tocsr()

    upper_bounds = np.array(
        [constraint.get("rhs", 1.0) for constraint in constraints],
        dtype=float,
    )

    if np.any(~np.isfinite(upper_bounds)) or np.any(upper_bounds < 0):
        raise ValueError("Constraint RHS values must be finite and non-negative.")

    variable_bounds = [(0.0, 1.0)] * edge_count

    result = linprog(
        c=objective,
        A_ub=matrix,
        b_ub=upper_bounds,
        bounds=variable_bounds,
        method="highs-ds",
    )

    if not result.success:
        raise RuntimeError(
            f"Fractional LP failed: {result.message}"
        )

    return {
        "success": result.success,
        "x": result.x,
        "objective": float(-result.fun),
        "message": result.message,
    }
