"""Solve a Level-7 primal SDP from the cached affine-block JSON export.

The program keeps every independent PSD block and affine coordinate. It only
compresses common null directions that are zero for the constant block and
every affine coefficient, then verifies the returned primal point in the
uncompressed coordinates.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import mosek
import numpy as np

from solve_bfss_level7_lower_native_mosek import face_reduce_blocks, unpack_lower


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
    solve_form: str,
    objective_direction: str,
) -> dict[str, Any]:
    model = json.loads(input_path.read_text(encoding="utf-8"))
    center_blocks = [np.asarray(block, dtype=np.float64) for block in model["CenterBlocks"]]
    origin_blocks = [np.asarray(block, dtype=np.float64) for block in model["OriginBlocks"]]
    gradients = [
        [np.asarray(block, dtype=np.float64) for block in variable_blocks]
        for variable_blocks in model["BlockGradients"]
    ]
    objective_gradient = np.asarray(model["ObjectiveGradient"], dtype=np.float64)
    coordinate_scales = np.asarray(model["ConstraintScales"], dtype=np.float64)
    reduced_center, reduced_origin, reduced_gradients, transforms, face_info = face_reduce_blocks(
        center_blocks, origin_blocks, gradients, face_tolerance
    )
    dimensions = [block.shape[0] for block in reduced_origin]
    entries = [
        (block_index, row, column)
        for block_index, dimension in enumerate(dimensions)
        for row in range(dimension)
        for column in range(row + 1)
    ]
    variable_count = len(objective_gradient)
    scalar_objective = objective_gradient * coordinate_scales
    seed_coordinates = np.asarray(model["SeedValues"], dtype=np.float64)
    log_path = output_prefix.with_suffix(".log")
    task_path = output_prefix.with_suffix(".ptf")

    with log_path.open("w", encoding="utf-8") as log_stream:
        def log_callback(text: str) -> None:
            log_stream.write(text)
            log_stream.flush()

        with mosek.Env() as environment, environment.Task(0, 0) as task:
            task.set_Stream(mosek.streamtype.log, log_callback)
            task.set_Stream(mosek.streamtype.msg, log_callback)
            task.appendvars(variable_count)
            task.putintparam(mosek.iparam.num_threads, 2)
            task.putdouparam(mosek.dparam.optimizer_max_time, 120.)
            task.appendcons(len(entries))
            task.appendbarvars(dimensions)
            task.putobjsense(
                mosek.objsense.minimize
                if objective_direction == "min"
                else mosek.objsense.maximize
            )
            for index in range(variable_count):
                task.putvarbound(index, mosek.boundkey.fr, -0.0, 0.0)
            task.putclist(list(range(variable_count)), scalar_objective.tolist())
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

            a_constraint: list[int] = []
            a_variable: list[int] = []
            a_value: list[float] = []
            bar_constraint: list[int] = []
            bar_block: list[int] = []
            bar_row: list[int] = []
            bar_column: list[int] = []
            bar_value: list[float] = []
            for constraint_index, (block_index, row, column) in enumerate(entries):
                coefficient = 1.0 if row == column else 0.5
                bar_constraint.append(constraint_index)
                bar_block.append(block_index)
                bar_row.append(row)
                bar_column.append(column)
                bar_value.append(coefficient)
                task.putconbound(
                    constraint_index,
                    mosek.boundkey.fx,
                    float(reduced_center[block_index][row, column]),
                    float(reduced_center[block_index][row, column]),
                )
                for variable_index in range(variable_count):
                    value = -coordinate_scales[variable_index] * reduced_gradients[
                        variable_index
                    ][block_index][row, column]
                    if value != 0.0:
                        a_constraint.append(constraint_index)
                        a_variable.append(variable_index)
                        a_value.append(float(value))
            task.putaijlist(a_constraint, a_variable, a_value)
            task.putbarablocktriplet(
                bar_constraint, bar_block, bar_row, bar_column, bar_value
            )
            task.writedata(str(task_path))
            task.optimize()
            task.solutionsummary(mosek.streamtype.msg)
            soltype = mosek.soltype.itr
            prosta = str(task.getprosta(soltype))
            solsta = str(task.getsolsta(soltype))
            primal_objective = float(task.getprimalobj(soltype))
            dual_objective = float(task.getdualobj(soltype))
            reduced_coordinates = np.asarray(task.getxx(soltype), dtype=np.float64)
            reduced_bar_blocks = [
                unpack_lower(task.getbarxj(soltype, block_index), dimension)
                for block_index, dimension in enumerate(dimensions)
            ]

    coordinate_delta = coordinate_scales * reduced_coordinates
    coordinates = seed_coordinates + coordinate_delta
    full_bar_blocks = [
        transforms[block_index] @ reduced_bar_blocks[block_index] @ transforms[block_index].T
        for block_index in range(len(dimensions))
    ]
    full_affine_blocks = [
        center_blocks[block_index]
        + sum(
            coordinate_delta[variable_index] * gradients[variable_index][block_index]
            for variable_index in range(variable_count)
        )
        for block_index in range(len(dimensions))
    ]
    reduced_affine_blocks = [
        reduced_center[block_index]
        + sum(
            coordinate_delta[variable_index] * reduced_gradients[variable_index][block_index]
            for variable_index in range(variable_count)
        )
        for block_index in range(len(dimensions))
    ]
    primal_residual = max(
        float(np.max(np.abs(reduced_bar_blocks[block_index] - reduced_affine_blocks[block_index])))
        for block_index in range(len(dimensions))
    )
    full_residual = max(
        float(np.max(np.abs(full_bar_blocks[block_index] - full_affine_blocks[block_index])))
        for block_index in range(len(dimensions))
    )
    min_reduced_eigenvalue = min(
        float(np.linalg.eigvalsh(block).min()) for block in reduced_bar_blocks
    )
    min_full_eigenvalue = min(
        float(np.linalg.eigvalsh(block).min()) for block in full_affine_blocks
    )
    candidate_k = float(model["CenterK"] + objective_gradient @ coordinate_delta)
    origin_candidate_k = float(model["OriginK"] + objective_gradient @ coordinates)
    raw_objective_difference = abs(
        primal_objective - (candidate_k - float(model["CenterK"]))
    )
    primal_feasible = (
        np.isfinite(candidate_k)
        and min_reduced_eigenvalue >= -1.0e-7
        and min_full_eigenvalue >= -1.0e-7
        and primal_residual < 1.0e-7
        and full_residual < 1.0e-7
        and raw_objective_difference < 1.0e-7
    )
    result = {
        "Level": model["Level"],
        "X2": model["X2"],
        "Status": (
            "native-primal-candidate-feasible"
            if primal_feasible
            else "native-primal-candidate-needs-review"
        ),
        "SolverConfiguration": "l7-native-primal-facial-reduction",
        "ObjectiveDirection": objective_direction,
        "CandidateRole": (
            "minimum-K primal feasible candidate"
            if objective_direction == "min"
            else "maximum-K primal feasible candidate"
        ),
        "InteriorSolveForm": solve_form,
        "Input": str(input_path),
        "Task": str(task_path),
        "MOSEKVersion": list(mosek.Env.getversion()),
        "MOSEKProblemStatus": prosta,
        "MOSEKSolutionStatus": solsta,
        "MOSEKPrimalObjective": primal_objective,
        "MOSEKDualObjective": dual_objective,
        "KPrimalCandidate": candidate_k,
        "KPrimalCandidateFromOrigin": origin_candidate_k,
        "OriginCenterObjectiveDifference": abs(candidate_k - origin_candidate_k),
        "MinReducedPrimalEigenvalue": min_reduced_eigenvalue,
        "MinFullPrimalEigenvalue": min_full_eigenvalue,
        "ReducedPrimalEqualityResidual": primal_residual,
        "FullPrimalEqualityResidual": full_residual,
        "RawPrimalObjectiveDifference": raw_objective_difference,
        "CoordinateScaleRange": [float(coordinate_scales.min()), float(coordinate_scales.max())],
        "Tolerance": tolerance,
        "MaxIterations": max_iterations,
        "FaceTolerance": face_tolerance,
        "FacialReduction": face_info,
        "Log": str(log_path),
    }
    archive: dict[str, np.ndarray] = {
        "coordinates": coordinates,
        "coordinate_delta": coordinate_delta,
        "reduced_coordinates": reduced_coordinates,
    }
    archive.update({f"bar_block_{index}": block for index, block in enumerate(full_bar_blocks)})
    archive.update(
        {f"reduced_bar_block_{index}": block for index, block in enumerate(reduced_bar_blocks)}
    )
    archive.update({f"face_transform_{index}": matrix for index, matrix in enumerate(transforms)})
    np.savez_compressed(output_prefix.with_suffix(".npz"), **archive)
    output_prefix.with_suffix(".json").write_text(
        json.dumps(result, indent=2, default=json_number), encoding="utf-8"
    )
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output-prefix", required=True, type=Path)
    parser.add_argument("--tolerance", type=float, default=1.0e-8)
    parser.add_argument("--max-iterations", type=int, default=10000)
    parser.add_argument("--face-tolerance", type=float, default=1.0e-12)
    parser.add_argument("--solve-form", choices=("free", "primal", "dual"), default="primal")
    parser.add_argument("--objective", choices=("min", "max"), default="min")
    args = parser.parse_args()
    result = solve(
        args.input,
        args.output_prefix,
        args.tolerance,
        args.max_iterations,
        args.face_tolerance,
        args.solve_form,
        args.objective,
    )
    print(json.dumps(result, indent=2, default=json_number))


if __name__ == "__main__":
    main()
