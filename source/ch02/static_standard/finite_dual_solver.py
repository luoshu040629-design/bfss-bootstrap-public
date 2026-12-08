"""Solve a cached Level-7 lower-bound dual SDP with the native MOSEK API."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import mosek
import numpy as np


def lower_triplets(matrix: np.ndarray) -> tuple[list[int], list[int], list[float]]:
    rows, columns = np.tril_indices(matrix.shape[0])
    values = matrix[rows, columns]
    nonzero = np.flatnonzero(values)
    return (
        rows[nonzero].astype(int).tolist(),
        columns[nonzero].astype(int).tolist(),
        values[nonzero].astype(float).tolist(),
    )


def unpack_lower(packed: list[float] | np.ndarray, dimension: int) -> np.ndarray:
    matrix = np.zeros((dimension, dimension), dtype=np.float64)
    offset = 0
    for column in range(dimension):
        for row in range(column, dimension):
            matrix[row, column] = packed[offset]
            matrix[column, row] = packed[offset]
            offset += 1
    return matrix


def trace_product(left: np.ndarray, right: np.ndarray) -> float:
    return float(np.einsum("ij,ji->", left, right))


def face_reduce_blocks(
    center_blocks: list[np.ndarray],
    origin_blocks: list[np.ndarray],
    gradients: list[list[np.ndarray]],
    tolerance: float,
) -> tuple[list[np.ndarray], list[np.ndarray], list[list[np.ndarray]], list[np.ndarray], list[dict[str, Any]]]:
    reduced_center: list[np.ndarray] = []
    reduced_origin: list[np.ndarray] = []
    reduced_gradients = [[None for _ in center_blocks] for _ in gradients]
    transforms: list[np.ndarray] = []
    face_info: list[dict[str, Any]] = []
    for block_index, origin_block in enumerate(origin_blocks):
        matrices = [origin_block] + [gradient[block_index] for gradient in gradients]
        _, singular_values, right_vectors = np.linalg.svd(np.vstack(matrices), full_matrices=True)
        cutoff = tolerance * max(float(singular_values[0]), 1.0)
        rank = int(np.count_nonzero(singular_values > cutoff))
        transform = right_vectors[:rank].T.copy()
        null_vectors = right_vectors[rank:].T
        null_residual = max(
            (float(np.linalg.norm(matrix @ null_vectors, ord=2)) if null_vectors.size else 0.0)
            for matrix in matrices
        )
        transforms.append(transform)
        reduced_center.append(transform.T @ center_blocks[block_index] @ transform)
        reduced_origin.append(transform.T @ origin_block @ transform)
        for variable_index, gradient in enumerate(gradients):
            reduced_gradients[variable_index][block_index] = transform.T @ gradient[block_index] @ transform
        face_info.append(
            {
                "original_dimension": int(origin_block.shape[0]),
                "reduced_dimension": rank,
                "cutoff": cutoff,
                "null_residual": null_residual,
                "singular_values": singular_values.tolist(),
            }
        )
    return reduced_center, reduced_origin, reduced_gradients, transforms, face_info


def json_number(value: Any) -> Any:
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.integer):
        return int(value)
    return value


def solve(
    input_path: Path,
    output_prefix: Path,
    tolerance: float,
    max_iterations: int,
    face_tolerance: float,
    objective_mode: str,
    solve_form: str,
) -> dict[str, Any]:
    model = json.loads(input_path.read_text(encoding="utf-8"))
    full_dimensions = [int(value) for value in model["BlockDimensions"]]
    center_blocks = [np.asarray(block, dtype=np.float64) for block in model["CenterBlocks"]]
    origin_blocks = [np.asarray(block, dtype=np.float64) for block in model["OriginBlocks"]]
    gradients = [
        [np.asarray(block, dtype=np.float64) for block in variable_blocks]
        for variable_blocks in model["BlockGradients"]
    ]
    objective_gradient = np.asarray(model["ObjectiveGradient"], dtype=np.float64)
    constraint_scales = np.asarray(model["ConstraintScales"], dtype=np.float64)
    reduced_center, _, reduced_gradients, face_transforms, face_info = face_reduce_blocks(
        center_blocks, origin_blocks, gradients, face_tolerance
    )
    dimensions = [int(block.shape[0]) for block in reduced_center]
    if objective_mode == "lower":
        search_objective_blocks = reduced_center
    else:
        search_objective_blocks = [np.eye(dimension, dtype=np.float64) for dimension in dimensions]
    log_path = output_prefix.with_suffix(".log")
    task_path = output_prefix.with_suffix(".ptf")

    with log_path.open("w", encoding="utf-8") as log_stream:
        def log_callback(text: str) -> None:
            log_stream.write(text)
            log_stream.flush()

        with mosek.Env() as environment, environment.Task(0, 0) as task:
            task.set_Stream(mosek.streamtype.log, log_callback)
            task.set_Stream(mosek.streamtype.msg, log_callback)
            task.putintparam(mosek.iparam.num_threads, 2)
            task.putdouparam(mosek.dparam.optimizer_max_time, 120.)
            task.appendcons(len(objective_gradient))
            task.appendbarvars(dimensions)
            task.putobjsense(mosek.objsense.minimize)
            task.putdouparam(mosek.dparam.intpnt_co_tol_pfeas, tolerance)
            task.putdouparam(mosek.dparam.intpnt_co_tol_dfeas, tolerance)
            task.putdouparam(mosek.dparam.intpnt_co_tol_rel_gap, tolerance)
            task.putdouparam(mosek.dparam.intpnt_co_tol_infeas, tolerance)
            task.putintparam(mosek.iparam.intpnt_max_iterations, max_iterations)
            refinement_parameter = getattr(
                mosek.iparam, "intpnt_max_num_refinement_steps", None
            )
            if refinement_parameter is not None:
                task.putintparam(refinement_parameter, 20)
            task.putintparam(
                mosek.iparam.intpnt_solve_form,
                int(getattr(mosek.solveform, solve_form)),
            )

            c_block: list[int] = []
            c_row: list[int] = []
            c_column: list[int] = []
            c_value: list[float] = []
            for block_index, block in enumerate(search_objective_blocks):
                rows, columns, values = lower_triplets(block)
                c_block.extend([block_index] * len(values))
                c_row.extend(rows)
                c_column.extend(columns)
                c_value.extend(values)
            task.putbarcblocktriplet(c_block, c_row, c_column, c_value)

            a_constraint: list[int] = []
            a_block: list[int] = []
            a_row: list[int] = []
            a_column: list[int] = []
            a_value: list[float] = []
            for variable_index in range(len(objective_gradient)):
                for block_index in range(len(dimensions)):
                    rows, columns, values = lower_triplets(
                        constraint_scales[variable_index] * reduced_gradients[variable_index][block_index]
                    )
                    a_constraint.extend([variable_index] * len(values))
                    a_block.extend([block_index] * len(values))
                    a_row.extend(rows)
                    a_column.extend(columns)
                    a_value.extend(values)
            task.putbarablocktriplet(a_constraint, a_block, a_row, a_column, a_value)
            for variable_index, value in enumerate(constraint_scales * objective_gradient):
                task.putconbound(variable_index, mosek.boundkey.fx, float(value), float(value))

            task.writedata(str(task_path))
            task.optimize()
            task.solutionsummary(mosek.streamtype.msg)
            soltype = mosek.soltype.itr
            prosta = str(task.getprosta(soltype))
            solsta = str(task.getsolsta(soltype))
            primal_objective = float(task.getprimalobj(soltype))
            dual_objective = float(task.getdualobj(soltype))
            reduced_bar_blocks = [unpack_lower(task.getbarxj(soltype, block_index), dimension)
                                  for block_index, dimension in enumerate(dimensions)]

    bar_blocks = [
        face_transforms[block_index] @ reduced_bar_blocks[block_index] @ face_transforms[block_index].T
        for block_index in range(len(dimensions))
    ]

    stationarity_vector = objective_gradient - np.asarray([
        sum(trace_product(gradients[variable_index][block_index], bar_blocks[block_index])
            for block_index in range(len(dimensions)))
        for variable_index in range(len(objective_gradient))
    ])
    center_trace = sum(trace_product(center_blocks[index], bar_blocks[index])
                       for index in range(len(dimensions)))
    origin_trace = sum(trace_product(origin_blocks[index], bar_blocks[index])
                       for index in range(len(dimensions)))
    center_lower = float(model["CenterK"] - center_trace)
    origin_lower = float(model["OriginK"] - origin_trace)
    min_eigenvalue = min(float(np.linalg.eigvalsh(block).min()) for block in reduced_bar_blocks)
    full_min_eigenvalue = min(float(np.linalg.eigvalsh(block).min()) for block in bar_blocks)
    stationarity = float(np.abs(stationarity_vector).max())
    relative_stationarity = float(
        (np.abs(stationarity_vector) / np.maximum(1.0, np.abs(objective_gradient))).max()
    )
    search_objective = sum(trace_product(search_objective_blocks[index], reduced_bar_blocks[index])
                           for index in range(len(dimensions)))
    objective_difference = abs(search_objective - primal_objective)
    verified = (
        solsta == "solsta.optimal"
        and relative_stationarity < 1.0e-10
        and min_eigenvalue >= -1.0e-9
        and abs(origin_lower - center_lower) < 1.0e-8
        and objective_difference < 1.0e-8
    )
    result = {
        "Level": model["Level"],
        "X2": model["X2"],
        "Status": "native-dual-certificate-validated" if verified else "certificate-residual-needs-review",
        "SolverConfiguration": model["SolverConfiguration"],
        "SearchObjective": objective_mode,
        "InteriorSolveForm": solve_form,
        "Input": str(input_path),
        "Task": str(task_path),
        "MOSEKVersion": list(mosek.Env.getversion()),
        "MOSEKProblemStatus": prosta,
        "MOSEKSolutionStatus": solsta,
        "MOSEKPrimalObjective": primal_objective,
        "MOSEKDualObjective": dual_objective,
        "KLowerDual": origin_lower,
        "KLowerCentered": center_lower,
        "OriginCenterDifference": abs(origin_lower - center_lower),
        "MinDualEigenvalue": min_eigenvalue,
        "FullMinDualEigenvalue": full_min_eigenvalue,
        "DualStationarityResidual": stationarity,
        "RelativeDualStationarityResidual": relative_stationarity,
        "RawPrimalObjectiveDifference": objective_difference,
        "Tolerance": tolerance,
        "MaxIterations": max_iterations,
        "FaceTolerance": face_tolerance,
        "FacialReduction": face_info,
        "Log": str(log_path),
    }
    archive_data: dict[str, np.ndarray] = {
        "stationarity_vector": stationarity_vector,
        "objective_gradient": objective_gradient,
        "constraint_scales": constraint_scales,
    }
    archive_data.update({f"bar_block_{index}": block for index, block in enumerate(bar_blocks)})
    archive_data.update({f"face_transform_{index}": matrix for index, matrix in enumerate(face_transforms)})
    np.savez_compressed(output_prefix.with_suffix(".npz"), **archive_data)
    output_prefix.with_suffix(".json").write_text(
        json.dumps(result, indent=2, default=json_number), encoding="utf-8"
    )
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output-prefix", required=True, type=Path)
    parser.add_argument("--tolerance", type=float, default=1.0e-10)
    parser.add_argument("--max-iterations", type=int, default=10000)
    parser.add_argument("--face-tolerance", type=float, default=1.0e-12)
    parser.add_argument("--objective", choices=("lower", "trace"), default="lower")
    parser.add_argument("--solve-form", choices=("free", "primal", "dual"), default="free")
    args = parser.parse_args()
    result = solve(
        args.input,
        args.output_prefix,
        args.tolerance,
        args.max_iterations,
        args.face_tolerance,
        args.objective,
        args.solve_form,
    )
    print(json.dumps(result, indent=2, default=json_number))


if __name__ == "__main__":
    main()
