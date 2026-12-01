"""Local web interface for the 2D HP protein-folding model."""

from __future__ import annotations

from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import random
import sys
import threading
import tracemalloc
from typing import Any
from urllib.parse import urlparse

from .cli import run_algorithm
from .genetic_algorithm import GeneticAlgorithmResult
from .hybrid_optimizer import HybridResult
from .optimizer_3d import run_3d_algorithm
from .sequence_processing import process_sequence
from .simulated_annealing import SimulatedAnnealingResult


_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_ALGORITHMS = {
    "sa": "simulated_annealing",
    "ga": "genetic_algorithm",
    "hybrid": "hybrid_ga_sa",
    "all": "all",
}
_PAGE_PATH = Path(__file__).with_name("web.html")
_OPTIMIZER_LOCK = threading.Lock()


def run_web_fold(request: Any) -> dict[str, Any]:
    # Kontrollon kërkesën web dhe kthen rezultatet e palosjes në JSON.
    """Validate a web request, run selected optimizers, and return JSON data."""
    if not isinstance(request, dict):
        raise ValueError("Kërkesa duhet të jetë objekt JSON.")

    sequence_input = request.get("sequence", "")
    length = request.get("length")
    if not isinstance(sequence_input, str):
        raise ValueError("Sekuenca duhet të jetë tekst.")
    sequence_input = sequence_input.strip()

    if sequence_input:
        if length is not None:
            raise ValueError("Jep sekuencën ose gjatësinë, jo të dyja.")
        sequence = process_sequence(sequence_input)
    else:
        if type(length) is not int or length < 1:
            raise ValueError("Gjatësia duhet të jetë numër i plotë pozitiv.")
        seed = request.get("seed", 0)
        if type(seed) is not int:
            raise ValueError("Seed duhet të jetë numër i plotë.")
        generator = random.Random(seed)
        sequence = process_sequence(
            "".join(generator.choice(_AMINO_ACIDS) for _ in range(length))
        )

    algorithm = request.get("algorithm", "all")
    if not isinstance(algorithm, str) or algorithm not in _ALGORITHMS:
        raise ValueError("Algoritmi duhet të jetë sa, ga, hybrid ose all.")
    max_evaluations = request.get("max_evaluations", 200)
    if type(max_evaluations) is not int or max_evaluations < 1:
        raise ValueError("Evaluimet maksimale duhet të jenë numër pozitiv.")
    seed = request.get("seed", 0)
    if type(seed) is not int:
        raise ValueError("Seed duhet të jetë numër i plotë.")
    dimension = request.get("dimension", "2d")
    if not isinstance(dimension, str) or dimension not in ("2d", "3d"):
        raise ValueError("Dimensioni duhet të jetë 2d ose 3d.")

    algorithm_names = ("sa", "ga", "hybrid") if algorithm == "all" else (algorithm,)
    results = []
    for selected_algorithm in algorithm_names:
        with _OPTIMIZER_LOCK:
            if dimension == "3d":
                if tracemalloc.is_tracing():
                    raise RuntimeError(
                        "Cannot measure peak memory while tracemalloc is already active."
                    )
                tracemalloc.start()
                try:
                    record_3d = run_3d_algorithm(
                        selected_algorithm,
                        sequence.hp_sequence,
                        max_evaluations=max_evaluations,
                        seed=seed,
                    )
                    _, peak_memory = tracemalloc.get_traced_memory()
                finally:
                    tracemalloc.stop()
                results.append(
                    {
                        "algorithm": record_3d.algorithm,
                        "status": record_3d.status,
                        "error": None,
                        "final_energy": record_3d.final_energy,
                        "best_energy": record_3d.best_energy,
                        "termination": record_3d.termination,
                        "runtime_seconds": record_3d.runtime_seconds,
                        "energy_evaluations": record_3d.energy_evaluations,
                        "peak_memory_bytes": peak_memory,
                        "generated_candidates": record_3d.generated_candidates,
                        "valid_candidates": record_3d.valid_candidates,
                        "invalid_candidates": record_3d.invalid_candidates,
                        "coordinates": [
                            list(coordinate)
                            for coordinate in record_3d.structure.coordinates
                        ],
                    }
                )
                continue

            record = run_algorithm(
                selected_algorithm,
                sequence,
                max_evaluations=max_evaluations,
                seed=seed,
            )
        result = record.result
        if isinstance(result, SimulatedAnnealingResult):
            final_energy = result.final_energy
        elif isinstance(result, HybridResult):
            final_energy = result.final_population_best_energy
        elif isinstance(result, GeneticAlgorithmResult):
            final_energy = result.best_energy
        else:
            final_energy = None
        results.append(
            {
                "algorithm": _ALGORITHMS[selected_algorithm],
                "status": record.status,
                "error": record.error,
                "final_energy": final_energy,
                "best_energy": None if result is None else result.best_energy,
                "termination": (
                    None if result is None else result.termination_reason
                ),
                "runtime_seconds": record.runtime_seconds,
                "energy_evaluations": record.energy_evaluations,
                "peak_memory_bytes": record.peak_memory_bytes,
                "generated_candidates": record.generated_candidates,
                "valid_candidates": record.valid_candidates,
                "invalid_candidates": record.invalid_candidates,
                "coordinates": (
                    None
                    if result is None
                    else [list(coordinate) for coordinate in result.best_structure.coordinates]
                ),
            }
        )

    return {
        "dimension": dimension,
        "amino_acid_sequence": sequence.amino_acid_sequence,
        "hp_sequence": sequence.hp_sequence,
        "residue_mapping": [
            {
                "index": index,
                "amino_acid": amino_acid,
                "hp": hp,
            }
            for index, (amino_acid, hp) in enumerate(
                zip(sequence.amino_acid_sequence, sequence.hp_sequence),
                start=1,
            )
        ],
        "results": results,
    }


class _WebHandler(BaseHTTPRequestHandler):
    server_version = "HPFoldingWeb/1.0"

    def do_GET(self) -> None:
        # Shërben faqen web për kërkesën GET.
        if urlparse(self.path).path not in ("/", "/index.html"):
            self.send_error(404)
            return
        try:
            page = _PAGE_PATH.read_bytes()
        except OSError as error:
            self.send_error(500, f"Could not read web interface: {error}")
            return
        self.send_response(200)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(page)))
        self.end_headers()
        self.wfile.write(page)

    def do_POST(self) -> None:
        # Përpunon kërkesën API dhe kthen rezultatet JSON.
        if urlparse(self.path).path != "/api/fold":
            self.send_error(404)
            return
        try:
            content_length = int(self.headers.get("Content-Length", "0"))
            if content_length < 1 or content_length > 65_536:
                raise ValueError("Madhësia e kërkesës nuk është e vlefshme.")
            request = json.loads(self.rfile.read(content_length))
            response = run_web_fold(request)
        except (ValueError, json.JSONDecodeError) as error:
            self._send_json({"error": str(error)}, status=400)
            return
        self._send_json(response)

    def _send_json(self, document: dict[str, Any], status: int = 200) -> None:
        # Dërgon përgjigjen JSON me kodin përkatës HTTP.
        body = json.dumps(document, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, format: str, *args: Any) -> None:
        # Regjistron kërkesat HTTP në daljen standarde të serverit.
        sys.stderr.write("%s - %s\n" % (self.address_string(), format % args))


def main() -> None:
    # Nis serverin lokal të ndërfaqes web.
    address = ("127.0.0.1", 8000)
    server = ThreadingHTTPServer(address, _WebHandler)
    print(f"HP folding web app: http://{address[0]}:{address[1]}")
    print("Press Ctrl+C to stop.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nWeb app stopped.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
