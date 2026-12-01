import unittest

from hp_folding.webapp import run_web_fold


class WebAppTests(unittest.TestCase):
    def test_fold_request_returns_sequence_mapping_and_coordinates(self):
        response = run_web_fold(
            {
                "sequence": "ACDE",
                "algorithm": "ga",
                "max_evaluations": 5,
                "seed": 12,
            }
        )

        self.assertEqual(response["amino_acid_sequence"], "ACDE")
        self.assertEqual(response["hp_sequence"], "HHPP")
        self.assertEqual(
            response["residue_mapping"][0],
            {"index": 1, "amino_acid": "A", "hp": "H"},
        )
        self.assertEqual(len(response["results"]), 1)
        result = response["results"][0]
        self.assertEqual(result["algorithm"], "genetic_algorithm")
        self.assertEqual(result["status"], "completed")
        self.assertIsNotNone(result["final_energy"])
        self.assertIsNotNone(result["best_energy"])
        self.assertGreaterEqual(result["peak_memory_bytes"], 0)
        self.assertEqual(len(result["coordinates"]), 4)

    def test_all_algorithms_include_comparison_metrics(self):
        response = run_web_fold(
            {
                "sequence": "ACDE",
                "algorithm": "all",
                "max_evaluations": 5,
                "seed": 12,
            }
        )

        self.assertEqual(
            [result["algorithm"] for result in response["results"]],
            ["simulated_annealing", "genetic_algorithm", "hybrid_ga_sa"],
        )
        for result in response["results"]:
            with self.subTest(algorithm=result["algorithm"]):
                self.assertIn("final_energy", result)
                self.assertIn("best_energy", result)
                self.assertIn("energy_evaluations", result)
                self.assertIn("runtime_seconds", result)
                self.assertIn("peak_memory_bytes", result)

    def test_fold_request_generates_requested_sequence_length(self):
        response = run_web_fold(
            {
                "length": 8,
                "algorithm": "ga",
                "max_evaluations": 5,
                "seed": 12,
            }
        )

        self.assertEqual(len(response["amino_acid_sequence"]), 8)
        self.assertEqual(len(response["hp_sequence"]), 8)
        self.assertEqual(len(response["results"][0]["coordinates"]), 8)

    def test_fold_request_rejects_conflicting_or_invalid_inputs(self):
        invalid_requests = (
            {"sequence": "ACDE", "length": 4},
            {"length": 0},
            {"sequence": "ACX"},
            {"sequence": "ACDE", "algorithm": []},
            {"sequence": "ACDE", "max_evaluations": True},
        )
        for request in invalid_requests:
            with self.subTest(request=request):
                with self.assertRaises(ValueError):
                    run_web_fold(request)


if __name__ == "__main__":
    unittest.main()
