"""Stochastic optimizers for the cubic-lattice 3D HP folding model."""

from __future__ import annotations

from dataclasses import dataclass
import math
import random
from time import perf_counter


Coordinate3D = tuple[int, int, int]
Direction3D = tuple[int, int, int]

_DIRECTIONS: tuple[Direction3D, ...] = (
    (1, 0, 0),
    (-1, 0, 0),
    (0, 1, 0),
    (0, -1, 0),
    (0, 0, 1),
    (0, 0, -1),
)
_ALGORITHM_NAMES = {
    "sa": "simulated_annealing",
    "ga": "genetic_algorithm",
    "hybrid": "hybrid_ga_sa",
}


@dataclass(frozen=True)
class ProteinStructure3D:
    """Ordered integer coordinates for a chain on a cubic lattice."""

    coordinates: tuple[Coordinate3D, ...]


@dataclass(frozen=True)
class Optimizer3DResult:
    """Best structure and measurements from one 3D optimizer run."""

    algorithm: str
    status: str
    structure: ProteinStructure3D
    best_energy: float
    final_energy: float
    energy_evaluations: int
    runtime_seconds: float
    termination: str
    generated_candidates: int
    valid_candidates: int
    invalid_candidates: int


def _add(first: Coordinate3D, second: Direction3D) -> Coordinate3D:
    # Mbledh koordinatën me vektorin e drejtimit në rrjetën 3D.
    return (
        first[0] + second[0],
        first[1] + second[1],
        first[2] + second[2],
    )


def _direction_genome(structure: ProteinStructure3D) -> tuple[Direction3D, ...]:
    # Kthen drejtimet relative të strukturës si gjenom.
    return tuple(
        (
            following[0] - current[0],
            following[1] - current[1],
            following[2] - current[2],
        )
        for current, following in zip(
            structure.coordinates, structure.coordinates[1:]
        )
    )


def _decode(genome: tuple[Direction3D, ...]) -> ProteinStructure3D | None:
    # Ndërton strukturën kubike dhe refuzon drejtimet ose pozicionet e pavlefshme.
    coordinates: list[Coordinate3D] = [(0, 0, 0)]
    occupied = {(0, 0, 0)}
    for direction in genome:
        if direction not in _DIRECTIONS:
            return None
        following = _add(coordinates[-1], direction)
        if following in occupied:
            return None
        coordinates.append(following)
        occupied.add(following)
    return ProteinStructure3D(tuple(coordinates))


def _random_structure(length: int, generator: random.Random) -> ProteinStructure3D:
    # Gjeneron ecje vetë-shmangëse të rastësishme në hapësirën 3D.
    """Build a random self-avoiding walk, restarting if it gets trapped."""
    for _ in range(max(50, min(500, length * 4))):
        coordinates: list[Coordinate3D] = [(0, 0, 0)]
        occupied = {(0, 0, 0)}
        while len(coordinates) < length:
            available = [
                _add(coordinates[-1], direction)
                for direction in _DIRECTIONS
                if _add(coordinates[-1], direction) not in occupied
            ]
            if not available:
                break
            following = generator.choice(available)
            coordinates.append(following)
            occupied.add(following)
        if len(coordinates) == length:
            return ProteinStructure3D(tuple(coordinates))

    # A straight chain is always a valid fallback if random walks repeatedly trap.
    return ProteinStructure3D(tuple((index, 0, 0) for index in range(length)))


def validate_structure_3d(
    structure: object,
    expected_length: int | None = None,
) -> bool:
    # Kontrollon lidhjet njësi dhe mungesën e mbivendosjeve në 3D.
    """Check cubic-lattice unit bonds and self-avoidance."""
    if not isinstance(structure, ProteinStructure3D):
        return False
    coordinates = structure.coordinates
    if expected_length is not None and len(coordinates) != expected_length:
        return False
    if not coordinates:
        return False
    if any(
        not isinstance(coordinate, tuple)
        or len(coordinate) != 3
        or any(type(axis) is not int for axis in coordinate)
        for coordinate in coordinates
    ):
        return False
    if len(set(coordinates)) != len(coordinates):
        return False
    return all(
        sum(abs(following[axis] - current[axis]) for axis in range(3)) == 1
        for current, following in zip(coordinates, coordinates[1:])
    )


def calculate_energy_3d(
    hp_sequence: str,
    structure: ProteinStructure3D,
    epsilon: float = 1.0,
) -> float:
    # Llogarit energjinë nga kontaktet H-H jo të njëpasnjëshme.
    """Return negative epsilon times the non-consecutive H-H contact count."""
    if not isinstance(hp_sequence, str):
        raise ValueError("hp_sequence must be a string containing only H and P.")
    normalized = "".join(hp_sequence.split()).upper()
    if not normalized or any(residue not in "HP" for residue in normalized):
        raise ValueError("hp_sequence must contain only H and P.")
    if not validate_structure_3d(structure, expected_length=len(normalized)):
        raise ValueError("structure must be a valid cubic-lattice chain.")
    if (
        isinstance(epsilon, bool)
        or not isinstance(epsilon, (int, float))
        or not math.isfinite(epsilon)
        or epsilon <= 0
    ):
        raise ValueError("epsilon must be a positive number.")

    coordinate_indices = {
        coordinate: index
        for index, coordinate in enumerate(structure.coordinates)
    }
    contacts = 0
    for index, (residue, coordinate) in enumerate(
        zip(normalized, structure.coordinates)
    ):
        if residue != "H":
            continue
        for direction in _DIRECTIONS:
            neighbor_index = coordinate_indices.get(_add(coordinate, direction))
            if (
                neighbor_index is not None
                and neighbor_index > index + 1
                and normalized[neighbor_index] == "H"
            ):
                contacts += 1
    return -float(epsilon) * contacts


def _rotate(
    vector: Coordinate3D,
    axis: int,
    quarter_turns: int,
) -> Coordinate3D:
    # Rrotullon vektorin rreth boshtit të zgjedhur kubik.
    x, y, z = vector
    for _ in range(quarter_turns):
        if axis == 0:
            x, y, z = x, -z, y
        elif axis == 1:
            x, y, z = z, y, -x
        else:
            x, y, z = -y, x, z
    return x, y, z


def _pivot_move(
    structure: ProteinStructure3D,
    generator: random.Random,
) -> ProteinStructure3D | None:
    # Rrotullon pjesën pas boshtit dhe verifikon strukturën e re.
    """Rotate a chain suffix by a quarter-turn around a cubic-lattice axis."""
    length = len(structure.coordinates)
    if length < 3:
        return None
    pivot_index = generator.randint(1, length - 2)
    axis = generator.randrange(3)
    turns = generator.choice((1, 2, 3))
    pivot = structure.coordinates[pivot_index]
    moved = list(structure.coordinates[: pivot_index + 1])
    for coordinate in structure.coordinates[pivot_index + 1 :]:
        relative = (
            coordinate[0] - pivot[0],
            coordinate[1] - pivot[1],
            coordinate[2] - pivot[2],
        )
        rotated = _rotate(relative, axis, turns)
        moved.append(_add(pivot, rotated))

    candidate = ProteinStructure3D(tuple(moved))
    return candidate if validate_structure_3d(candidate, expected_length=length) else None


def _random_neighbor(
    structure: ProteinStructure3D,
    generator: random.Random,
) -> tuple[ProteinStructure3D | None, int, int]:
    # Propozon fqinjë duke provuar rrotullime të vlefshme.
    generated = 0
    for _ in range(20):
        generated += 1
        candidate = _pivot_move(structure, generator)
        if candidate is not None:
            return candidate, generated, generated - 1
    return None, generated, generated


def _run_sa(
    hp_sequence: str,
    initial: ProteinStructure3D,
    max_evaluations: int,
    generator: random.Random,
) -> tuple[ProteinStructure3D, float, float, int, str, int, int, int]:
    # Përmirëson strukturën me Simulated Annealing në rrjetë 3D.
    current = initial
    current_energy = calculate_energy_3d(hp_sequence, current)
    evaluations = 1
    best = current
    best_energy = current_energy
    temperature = 2.0
    attempts = 0
    max_attempts = max_evaluations * 30
    generated_candidates = 1
    valid_candidates = 1
    invalid_candidates = 0

    while evaluations < max_evaluations and attempts < max_attempts:
        attempts += 1
        candidate, generated, invalid = _random_neighbor(current, generator)
        generated_candidates += generated
        invalid_candidates += invalid
        if candidate is None:
            continue
        valid_candidates += 1
        candidate_energy = calculate_energy_3d(hp_sequence, candidate)
        evaluations += 1
        difference = candidate_energy - current_energy
        if difference <= 0 or generator.random() < math.exp(-difference / temperature):
            current = candidate
            current_energy = candidate_energy
        if candidate_energy < best_energy:
            best = candidate
            best_energy = candidate_energy
        temperature = max(0.01, temperature * 0.995)

    termination = (
        "evaluation_budget"
        if evaluations >= max_evaluations
        else "no_valid_moves"
    )
    return (
        best,
        best_energy,
        current_energy,
        evaluations,
        termination,
        generated_candidates,
        valid_candidates,
        invalid_candidates,
    )


def _select_parent(
    population: list[tuple[tuple[Direction3D, ...], ProteinStructure3D, float]],
    generator: random.Random,
) -> tuple[tuple[Direction3D, ...], ProteinStructure3D, float]:
    # Zgjedh prindin me energjinë më të mirë në turne.
    contestants = generator.sample(population, min(3, len(population)))
    return min(contestants, key=lambda individual: individual[2])


def _child_genome(
    first: tuple[Direction3D, ...],
    second: tuple[Direction3D, ...],
    generator: random.Random,
) -> tuple[Direction3D, ...]:
    # Krijon gjenom pasardhës me kryqëzim dhe mutacion.
    if len(first) != len(second):
        raise ValueError("Parent direction genomes must have equal lengths.")
    if len(first) > 1 and generator.random() < 0.8:
        cut = generator.randrange(1, len(first))
        child = list(first[:cut] + second[cut:])
    else:
        child = list(first)

    mutation_rate = 1.0 / max(1, len(child))
    for index, direction in enumerate(child):
        if generator.random() < mutation_rate:
            alternatives = [candidate for candidate in _DIRECTIONS if candidate != direction]
            child[index] = generator.choice(alternatives)
    return tuple(child)


def _run_ga(
    hp_sequence: str,
    max_evaluations: int,
    generator: random.Random,
) -> tuple[ProteinStructure3D, float, int, int, int, int]:
    # Ekzekuton algoritmin gjenetik për konfigurime 3D.
    population_size = min(20, max_evaluations)
    population: list[
        tuple[tuple[Direction3D, ...], ProteinStructure3D, float]
    ] = []
    evaluations = 0
    generated_candidates = 0
    valid_candidates = 0
    invalid_candidates = 0
    for _ in range(population_size):
        generated_candidates += 1
        structure = _random_structure(len(hp_sequence), generator)
        valid_candidates += 1
        energy = calculate_energy_3d(hp_sequence, structure)
        population.append((_direction_genome(structure), structure, energy))
        evaluations += 1

    best = min(population, key=lambda individual: individual[2])
    attempts_limit = max(100, max_evaluations * 10)
    while evaluations < max_evaluations:
        next_population = [min(population, key=lambda individual: individual[2])]
        attempts = 0
        while (
            len(next_population) < population_size
            and evaluations < max_evaluations
            and attempts < attempts_limit
        ):
            attempts += 1
            first = _select_parent(population, generator)
            second = _select_parent(population, generator)
            genome = _child_genome(first[0], second[0], generator)
            generated_candidates += 1
            structure = _decode(genome)
            if structure is None:
                invalid_candidates += 1
                continue
            valid_candidates += 1
            energy = calculate_energy_3d(hp_sequence, structure)
            evaluations += 1
            next_population.append((genome, structure, energy))
        if len(next_population) == 1:
            break
        population = next_population
        generation_best = min(population, key=lambda individual: individual[2])
        if generation_best[2] < best[2]:
            best = generation_best

    return (
        best[1],
        best[2],
        evaluations,
        generated_candidates,
        valid_candidates,
        invalid_candidates,
    )


def run_3d_algorithm(
    algorithm: str,
    hp_sequence: str,
    *,
    max_evaluations: int = 200,
    seed: int = 0,
) -> Optimizer3DResult:
    # Nis SA, GA ose hibridin dhe mat rezultatin 3D.
    """Run SA, GA, or a sequential GA + SA hybrid on a cubic lattice."""
    if not isinstance(hp_sequence, str):
        raise ValueError("hp_sequence must be a string containing only H and P.")
    normalized = "".join(hp_sequence.split()).upper()
    if not normalized or any(residue not in "HP" for residue in normalized):
        raise ValueError("hp_sequence must contain only H and P.")
    if not isinstance(algorithm, str) or algorithm not in _ALGORITHM_NAMES:
        raise ValueError(f"Unknown 3D algorithm: {algorithm}")
    if type(max_evaluations) is not int or max_evaluations < 1:
        raise ValueError("max_evaluations must be a positive integer.")
    if type(seed) is not int:
        raise ValueError("seed must be an integer.")

    generator = random.Random(seed)
    started = perf_counter()
    if algorithm == "sa":
        initial = _random_structure(len(normalized), generator)
        (
            best,
            best_energy,
            final_energy,
            evaluations,
            termination,
            generated_candidates,
            valid_candidates,
            invalid_candidates,
        ) = _run_sa(
            normalized,
            initial,
            max_evaluations,
            generator,
        )
    elif algorithm == "ga":
        (
            best,
            best_energy,
            evaluations,
            generated_candidates,
            valid_candidates,
            invalid_candidates,
        ) = _run_ga(
            normalized,
            max_evaluations,
            generator,
        )
        final_energy = best_energy
        termination = "evaluation_budget"
    else:
        ga_budget = max(1, (max_evaluations + 1) // 2)
        sa_budget = max_evaluations - ga_budget
        (
            best,
            best_energy,
            evaluations,
            generated_candidates,
            valid_candidates,
            invalid_candidates,
        ) = _run_ga(
            normalized,
            ga_budget,
            generator,
        )
        final_energy = best_energy
        termination = "evaluation_budget"
        if sa_budget:
            (
                refined,
                refined_energy,
                final_energy,
                sa_evaluations,
                termination,
                sa_generated,
                sa_valid,
                sa_invalid,
            ) = _run_sa(
                    normalized,
                    best,
                    sa_budget,
                    random.Random(generator.getrandbits(64)),
                )
            evaluations += sa_evaluations
            generated_candidates += sa_generated
            valid_candidates += sa_valid
            invalid_candidates += sa_invalid
            if refined_energy < best_energy:
                best, best_energy = refined, refined_energy

    return Optimizer3DResult(
        algorithm=_ALGORITHM_NAMES[algorithm],
        status="completed",
        structure=best,
        best_energy=best_energy,
        final_energy=final_energy,
        energy_evaluations=evaluations,
        runtime_seconds=perf_counter() - started,
        termination=termination,
        generated_candidates=generated_candidates,
        valid_candidates=valid_candidates,
        invalid_candidates=invalid_candidates,
    )
