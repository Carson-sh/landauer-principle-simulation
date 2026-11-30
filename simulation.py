#!/usr/bin/env python3
"""Stochastic Landauer-erasure simulation.

This is a documented implementation of the model and protocol described in
the accompanying research project. It is not guaranteed to be bit-for-bit
identical to the original working script or its random-number stream.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

KBT = 1.0
GAMMA = 1.0
DT = 0.001
A_INITIAL = 8.0
A_LOW = 2.2
TILT_MAX = 2.0
B_FACTOR = 2.0
PARTICLES_DEFAULT = 1000
RUNS_DEFAULT = 20
TAU_DEFAULT = 50.0
RELAXATION_STEPS = 500
LANDAUER_LIMIT = np.log(2.0)


@dataclass(frozen=True)
class RunResult:
    heat_kbt: float
    success_rate: float


def force(x: np.ndarray, a: float, tilt: float) -> np.ndarray:
    """Total force for U(x) = a*x^4 - 2*a*x^2 - tilt*x."""
    b = B_FACTOR * a
    return -4.0 * a * x**3 + 2.0 * b * x + tilt


def linear_schedule(start: float, end: float, fraction: float) -> float:
    return start + (end - start) * fraction


def run_erasure(
    rng: np.random.Generator,
    particles: int,
    tau: float,
) -> RunResult:
    """Run one ensemble erasure protocol and return mean heat per particle.

    The heat-like integral uses a midpoint force:
        Q = sum 0.5 * (F_start + F_end) * delta_x.
    The force includes both the double-well and tilt contributions.
    """
    x = np.concatenate(
        (
            np.full(particles // 2, -1.0),
            np.full(particles - particles // 2, 1.0),
        )
    )
    rng.shuffle(x)

    noise_scale = np.sqrt(2.0 * KBT * DT / GAMMA)

    # Initial relaxation at the symmetric, high-barrier potential.
    for _ in range(RELAXATION_STEPS):
        f = force(x, A_INITIAL, 0.0)
        x += (f / GAMMA) * DT + noise_scale * rng.standard_normal(particles)

    # Four protocol stages: (duration in units of tau, a_start, a_end,
    # tilt_start, tilt_end).
    stages = (
        (0.1, A_INITIAL, A_LOW, 0.0, 0.0),
        (1.0, A_LOW, A_LOW, 0.0, TILT_MAX),
        (0.1, A_LOW, A_INITIAL, TILT_MAX, TILT_MAX),
        (0.1, A_INITIAL, A_INITIAL, TILT_MAX, 0.0),
    )

    total_heat = 0.0

    for duration_factor, a0, a1, tilt0, tilt1 in stages:
        steps = int(round(duration_factor * tau / DT))
        if steps < 1:
            raise ValueError("Each protocol stage must contain at least one step.")

        for step in range(steps):
            fraction_start = step / steps
            fraction_end = (step + 1) / steps

            a_start = linear_schedule(a0, a1, fraction_start)
            a_end = linear_schedule(a0, a1, fraction_end)
            tilt_start = linear_schedule(tilt0, tilt1, fraction_start)
            tilt_end = linear_schedule(tilt0, tilt1, fraction_end)

            x_start = x.copy()
            f_start = force(x_start, a_start, tilt_start)

            x = x_start + (f_start / GAMMA) * DT
            x += noise_scale * rng.standard_normal(particles)

            f_end = force(x, a_end, tilt_end)
            dx = x - x_start
            total_heat += np.sum(0.5 * (f_start + f_end) * dx)

    heat_per_particle = total_heat / particles
    success_rate = float(np.mean(x > 0.0))
    return RunResult(heat_per_particle, success_rate)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=int, default=RUNS_DEFAULT)
    parser.add_argument("--particles", type=int, default=PARTICLES_DEFAULT)
    parser.add_argument("--tau", type=float, default=TAU_DEFAULT)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/simulation_output.csv"),
        help="Path for per-run output CSV.",
    )
    args = parser.parse_args()

    if args.runs < 1 or args.particles < 2 or args.tau <= 0:
        parser.error("--runs and --tau must be positive; --particles must be at least 2.")

    seed_sequence = np.random.SeedSequence(args.seed)
    child_seeds = seed_sequence.spawn(args.runs)
    results: list[RunResult] = []

    for run_index, child_seed in enumerate(child_seeds, start=1):
        rng = np.random.default_rng(child_seed)
        result = run_erasure(rng, args.particles, args.tau)
        results.append(result)
        print(
            f"Run {run_index:02d}/{args.runs}: "
            f"heat={result.heat_kbt:.6f} kBT, "
            f"success={100.0 * result.success_rate:.2f}%"
        )

    heats = np.array([r.heat_kbt for r in results])
    success_rates = np.array([r.success_rate for r in results])
    mean_heat = float(np.mean(heats))
    sd_heat = float(np.std(heats, ddof=1)) if len(heats) > 1 else 0.0
    sem_heat = sd_heat / np.sqrt(len(heats))
    mean_success = float(np.mean(success_rates))
    percent_difference = 100.0 * abs(mean_heat - LANDAUER_LIMIT) / LANDAUER_LIMIT

    print("\nSummary")
    print(f"Mean heat: {mean_heat:.6f} kBT")
    print(f"Standard deviation: {sd_heat:.6f} kBT")
    print(f"Standard error: {sem_heat:.6f} kBT")
    print(f"Mean success rate: {100.0 * mean_success:.2f}%")
    print(f"Landauer limit: {LANDAUER_LIMIT:.6f} kBT")
    print(f"Relative difference: {percent_difference:.2f}%")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["run", "heat_kBT", "success_rate"])
        for i, result in enumerate(results, start=1):
            writer.writerow([i, f"{result.heat_kbt:.10f}", f"{result.success_rate:.8f}"])

    print(f"\nPer-run data saved to: {args.output}")


if __name__ == "__main__":
    main()
